//! Alignment summary statistics, equivalent to Picard `CollectAlignmentSummaryMetrics`.
//!
//! Ported from Picard 3.5.0 `AlignmentSummaryMetricsCollector` (and htsjdk 5.0.0).
//!
//! Differences with Picard:
//! - Without a reference Picard reports the mismatch based fields as 0; here they
//!   are `null`, so they can not be mistaken for a perfect alignment.
//! - Picard aborts when an input has reads but none of them passes the vendor
//!   quality filter; here the metrics are just reported as 0.
//! - Bisulfite sequencing mode, `COLLECT_ALIGNMENT_INFORMATION=false` and custom
//!   adapters or expected orientations are not supported.

use std::ops::AddAssign;
use std::sync::{Arc, LazyLock};

use noodles::sam::Header;
use noodles::sam::alignment::Record;
use noodles::sam::alignment::record::Flags;
use noodles::sam::alignment::record::cigar::Op;
use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::sam::alignment::record::data::field::Tag;
use serde::Serialize;

use crate::constants::StatisticKind;
use crate::error::AppError;
use crate::histogram::Histogram;
use crate::insert_size_stats::{PairOrientation, pair_orientation};
use crate::record_view::{Needs, RecordView, TagValue};
use crate::statistic::Statistic;
use crate::stats_context::{ReferenceCache, StatsContext};

/// Minimum mapping quality for a read to be considered high quality.
const MAPPING_QUALITY_THRESHOLD: u8 = 20;
/// Minimum base quality for the `PF_HQ_ALIGNED_Q20_BASES` count.
const BASE_QUALITY_THRESHOLD: u8 = 20;
/// Mapping quality reported when it is not available (Picard returns 255).
const MISSING_MAPPING_QUALITY: u8 = 255;
/// A cycle is bad when at least this fraction of the reads has a no-call on it.
const BAD_CYCLE_FRACTION: f64 = 0.8;
/// Length of the read prefix matched against the adapters.
const ADAPTER_MATCH_LENGTH: usize = 16;
/// Maximum number of mismatches allowed when matching an adapter.
const MAX_ADAPTER_ERRORS: usize = 1;
/// Pair orientations not considered chimeric (Picard default).
const EXPECTED_ORIENTATIONS: [PairOrientation; 1] = [PairOrientation::FR];

/// Default adapters of Picard 3.5.0 (`AdapterUtility.DEFAULT_ADAPTER_SEQUENCE`):
/// the 5' and 3' adapters of the Illumina single end, paired end and indexed pairs.
const ADAPTERS: [&[u8]; 6] = [
    // SINGLE_END
    b"AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT",
    b"AGATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG",
    // PAIRED_END
    b"AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT",
    b"AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG",
    // INDEXED
    b"AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT",
    b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCACNNNNNNNNATCTCGTATGCCGTCTTCTGCTTG",
];

pub(crate) fn is_no_call(base: u8) -> bool {
    matches!(base, b'N' | b'n' | b'.')
}

fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            other => *other,
        })
        .collect()
}

/// All the k-mers of the adapters (and their reverse complements) with at most
/// `MAX_ADAPTER_ERRORS` no-calls, as Picard `AdapterUtility` builds them.
static ADAPTER_KMERS: LazyLock<Vec<Vec<u8>>> = LazyLock::new(|| {
    let mut kmers: Vec<Vec<u8>> = ADAPTERS
        .iter()
        .flat_map(|adapter| adapter.windows(ADAPTER_MATCH_LENGTH))
        .filter(|kmer| kmer.iter().filter(|&&b| is_no_call(b)).count() <= MAX_ADAPTER_ERRORS)
        .flat_map(|kmer| [kmer.to_vec(), reverse_complement(kmer)])
        .collect();
    kmers.sort();
    kmers.dedup();
    kmers
});

/// IUPAC bit mask of every byte, as htsjdk `SequenceUtil` defines it (0 for anything else).
static BASE_MASKS: [u8; 256] = {
    const A: u8 = 1;
    const C: u8 = 2;
    const G: u8 = 4;
    const T: u8 = 8;
    let mut masks = [0u8; 256];
    let codes: [(u8, u8); 16] = [
        (b'A', A),
        (b'C', C),
        (b'G', G),
        (b'T', T),
        (b'M', A | C),
        (b'R', A | G),
        (b'W', A | T),
        (b'S', C | G),
        (b'Y', C | T),
        (b'K', G | T),
        (b'V', A | C | G),
        (b'H', A | C | T),
        (b'D', A | G | T),
        (b'B', C | G | T),
        (b'N', A | C | G | T),
        (b'.', A | C | G | T),
    ];
    let mut i = 0;
    while i < codes.len() {
        let (code, mask) = codes[i];
        masks[code as usize] = mask;
        masks[code.to_ascii_lowercase() as usize] = mask;
        i += 1;
    }
    masks
};

/// Port of htsjdk `SequenceUtil.basesEqual`: case insensitive, IUPAC aware.
#[inline]
fn bases_equal(lhs: u8, rhs: u8) -> bool {
    // htsjdk only knows the 7-bit ASCII range
    (lhs == rhs && lhs < 127)
        || (lhs < 127 && rhs < 127 && BASE_MASKS[usize::from(lhs)] == BASE_MASKS[usize::from(rhs)])
}

/// Port of htsjdk `SequenceUtil.complement`.
fn complement(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        b'a' => b't',
        b'c' => b'g',
        b'g' => b'c',
        b't' => b'a',
        other => other,
    }
}

/// Port of Picard `AdapterUtility.isAdapterSequence`: whether the first
/// `ADAPTER_MATCH_LENGTH` bases of the read (or of its reverse complement)
/// match an adapter k-mer.
fn is_adapter_sequence(read: &[u8], reverse_complement_read: bool) -> bool {
    if read.len() < ADAPTER_MATCH_LENGTH {
        return false;
    }

    ADAPTER_KMERS.iter().any(|kmer| {
        let mut errors = 0;
        for (i, &adapter_base) in kmer.iter().enumerate() {
            let base = if reverse_complement_read {
                complement(read[read.len() - i - 1])
            } else {
                read[i]
            };
            if !bases_equal(base, adapter_base) {
                errors += 1;
                if errors > MAX_ADAPTER_ERRORS {
                    break;
                }
            }
        }
        errors <= MAX_ADAPTER_ERRORS
    })
}

/// Port of Picard `AdapterUtility.isAdapter`: only unmapped reads, or reads
/// mapped with a mapping quality of 0, are checked.
fn is_adapter(flags: Flags, mapq: u8, bases: &[u8]) -> bool {
    if !flags.is_unmapped() && mapq != 0 {
        return false;
    }
    let reverse_complement_read = !flags.is_unmapped() && flags.is_reverse_complemented();
    is_adapter_sequence(bases, reverse_complement_read)
}

/// 1-based sequencing cycle of a read position (Picard `CoordMath.getCycle`).
fn cycle(is_reverse: bool, read_length: usize, index: usize) -> u64 {
    if is_reverse {
        (read_length - index) as u64
    } else {
        (index + 1) as u64
    }
}

fn ratio(numerator: u64, denominator: u64) -> f64 {
    if denominator == 0 {
        0.0
    } else {
        numerator as f64 / denominator as f64
    }
}

fn mapping_quality(record: &dyn Record) -> Result<u8, AppError> {
    Ok(record
        .mapping_quality()
        .transpose()?
        .map_or(MISSING_MAPPING_QUALITY, |mq| mq.get()))
}

/// The tags used by the alignment summary metrics, found in a single scan.
#[derive(Debug, Default, PartialEq)]
struct Tags<'a> {
    /// `XN:i:1`: Illumina noise read.
    noise: bool,
    /// `MQ`: mate mapping quality.
    mate_mapping_quality: Option<i64>,
    /// `SA`: the read has supplementary alignments.
    supplementary_alignments: bool,
    /// `MC`: mate CIGAR.
    mate_cigar: Option<TagValue<'a>>,
}

const NOISE_TAG: Tag = Tag::new(b'X', b'N');

fn scan_tags<'a>(view: &'a RecordView<'_>) -> Tags<'a> {
    let [noise, mate_mapq, sa, mate_cigar] = view.tags([
        NOISE_TAG,
        Tag::MATE_MAPPING_QUALITY,
        Tag::OTHER_ALIGNMENTS,
        Tag::MATE_CIGAR,
    ]);
    Tags {
        noise: noise.and_then(|value| value.as_int()) == Some(1),
        mate_mapping_quality: mate_mapq.and_then(|value| value.as_int()),
        supplementary_alignments: sa.is_some(),
        mate_cigar,
    }
}

/// Everything the metrics need from a CIGAR, computed in a single pass.
#[derive(Debug, Default, PartialEq)]
struct CigarSummary {
    /// Read bases that are not clipped (`M`, `I`, `=`, `X`).
    unclipped_bases: u64,
    soft_clipped_bases: u64,
    hard_clipped_bases: u64,
    indel_events: u64,
    /// Port of Picard `get3PrimeSoftClippedBases`.
    three_prime_soft_clipped_bases: u64,
}

fn summarize_cigar(cigar: &[Op], is_reverse: bool) -> CigarSummary {
    let mut summary = CigarSummary::default();

    for op in cigar {
        let len = op.len() as u64;
        match op.kind() {
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                summary.unclipped_bases += len
            }
            Kind::Insertion => {
                summary.unclipped_bases += len;
                summary.indel_events += 1;
            }
            Kind::Deletion => summary.indel_events += 1,
            Kind::SoftClip => summary.soft_clipped_bases += len,
            Kind::HardClip => summary.hard_clipped_bases += len,
            Kind::Skip | Kind::Pad => {}
        }
    }

    // Soft clips found after a non clipping operation, walking towards the 3' end
    let mut found_non_clipping = false;
    let mut walk = |op: &Op| {
        let is_clipping = matches!(op.kind(), Kind::SoftClip | Kind::HardClip);
        if !is_clipping {
            found_non_clipping = true;
        } else if found_non_clipping && op.kind() == Kind::SoftClip {
            summary.three_prime_soft_clipped_bases += op.len() as u64;
        }
    };
    if is_reverse {
        cigar.iter().rev().for_each(&mut walk);
    } else {
        cigar.iter().for_each(&mut walk);
    }

    summary
}

/// Port of Picard `ChimeraUtil.isChimeric` for a mapped pair.
fn is_chimeric_pair(
    record: &dyn Record,
    cigar: &[Op],
    header: &Header,
    has_supplementary_alignments: bool,
    mate_cigar: Option<&[u8]>,
    max_insert_size: u64,
) -> Result<bool, AppError> {
    let insert_size = u64::from(record.template_length()?.unsigned_abs());
    let reference_id = record.reference_sequence_id(header).transpose()?;
    let mate_reference_id = record.mate_reference_sequence_id(header).transpose()?;

    Ok(insert_size > max_insert_size
        || reference_id != mate_reference_id
        || !EXPECTED_ORIENTATIONS.contains(&pair_orientation(record, cigar, mate_cigar)?)
        || has_supplementary_alignments)
}

/// Metrics of a single category of reads.
#[derive(Debug, PartialEq, Clone, Default)]
struct AsmCategory {
    total_reads: u64,
    pf_reads: u64,
    pf_noise_reads: u64,
    pf_reads_aligned: u64,
    pf_aligned_bases: u64,
    pf_hq_aligned_reads: u64,
    pf_hq_aligned_bases: u64,
    pf_hq_aligned_q20_bases: u64,
    mismatches: u64,
    hq_mismatches: u64,
    hq_mismatch_histogram: Histogram,
    indels: u64,
    read_length_histogram: Histogram,
    reads_aligned_in_pairs: u64,
    pf_reads_improper_pairs: u64,
    positive_strand_reads: u64,
    chimeras: u64,
    chimeras_denominator: u64,
    adapter_reads: u64,
    /// Unclipped read bases (`M`, `I`, `=`, `X`) of the PF reads.
    pf_aligned_query_bases: u64,
    soft_clipped_bases: u64,
    hard_clipped_bases: u64,
    reads_with_3prime_softclip: u64,
    bases_3prime_softclip: u64,
    /// Number of no-calls (and, for aligned reads, mismatches) per cycle.
    bad_cycle_histogram: Histogram,
}

impl AsmCategory {
    fn add_view(
        &mut self,
        view: &RecordView<'_>,
        header: &Header,
        reference: Option<&[u8]>,
        max_insert_size: u64,
    ) -> Result<(), AppError> {
        let flags = view.flags;
        let mapq = mapping_quality(view.record)?;
        let cigar = summarize_cigar(view.cigar, flags.is_reverse_complemented());

        self.collect_read_data(view, mapq, &cigar, header, max_insert_size)?;
        self.collect_quality_data(view, mapq, &cigar, reference)?;

        Ok(())
    }

    fn collect_read_data(
        &mut self,
        view: &RecordView<'_>,
        mapq: u8,
        cigar: &CigarSummary,
        header: &Header,
        max_insert_size: u64,
    ) -> Result<(), AppError> {
        let flags = view.flags;
        let bases = view.bases;

        self.total_reads += 1;

        if flags.is_qc_fail() {
            return Ok(());
        }

        let tags = scan_tags(view);

        self.pf_reads += 1;
        if tags.noise {
            self.pf_noise_reads += 1;
        }

        // Read lengths (and thus the clipping denominators) are only for PF reads
        self.read_length_histogram.increment(bases.len() as u64);
        self.pf_aligned_query_bases += cigar.unclipped_bases;

        if is_adapter(flags, mapq, bases) {
            self.adapter_reads += 1;
        }

        self.hard_clipped_bases += cigar.hard_clipped_bases;

        if flags.is_unmapped() {
            return Ok(());
        }

        self.soft_clipped_bases += cigar.soft_clipped_bases;
        if cigar.three_prime_soft_clipped_bases > 0 {
            self.reads_with_3prime_softclip += 1;
            self.bases_3prime_softclip += cigar.three_prime_soft_clipped_bases;
        }

        self.pf_reads_aligned += 1;
        if flags.is_segmented() && !flags.is_properly_segmented() {
            self.pf_reads_improper_pairs += 1;
        }
        if !flags.is_reverse_complemented() {
            self.positive_strand_reads += 1;
        }

        if flags.is_segmented() && !flags.is_mate_unmapped() {
            self.reads_aligned_in_pairs += 1;

            // Both ends must have a good mapping quality (when the mate one is known)
            let both_hq = tags.mate_mapping_quality.is_none_or(|mate_mapq| {
                mate_mapq >= i64::from(MAPPING_QUALITY_THRESHOLD)
                    && mapq >= MAPPING_QUALITY_THRESHOLD
            });
            if both_hq {
                self.chimeras_denominator += 1;
                if is_chimeric_pair(
                    view.record,
                    view.cigar,
                    header,
                    tags.supplementary_alignments,
                    tags.mate_cigar.as_ref().and_then(TagValue::as_bytes),
                    max_insert_size,
                )? {
                    self.chimeras += 1;
                }
            }
        } else if mapq >= MAPPING_QUALITY_THRESHOLD {
            // Fragments, or pairs with one end unmapped: chimeras within the read
            self.chimeras_denominator += 1;
            if tags.supplementary_alignments {
                self.chimeras += 1;
            }
        }

        Ok(())
    }

    fn collect_quality_data(
        &mut self,
        view: &RecordView<'_>,
        mapq: u8,
        cigar: &CigarSummary,
        reference: Option<&[u8]>,
    ) -> Result<(), AppError> {
        let flags = view.flags;
        let bases = view.bases;
        let is_reverse = flags.is_reverse_complemented();
        let read_length = bases.len();

        // Not aligned PF reads: just look for no-calls
        if flags.is_unmapped() || flags.is_qc_fail() {
            for (i, _) in bases.iter().enumerate().filter(|(_, b)| is_no_call(**b)) {
                self.bad_cycle_histogram
                    .increment(cycle(is_reverse, read_length, i));
            }
            return Ok(());
        }

        let hq = mapq >= MAPPING_QUALITY_THRESHOLD;
        if hq {
            self.pf_hq_aligned_reads += 1;
        }

        let qualities = view.quality_scores;

        let Some(alignment_start) = view.record.alignment_start().transpose()? else {
            return Ok(());
        };

        let mut read_index = 0usize;
        let mut ref_index = alignment_start.get() - 1;
        let mut mismatches = 0u64;
        let mut hq_mismatches = 0u64;

        for op in view.cigar {
            let len = op.len();
            match op.kind() {
                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                    // Picard stops at the end of the reference (and so at the end of the read)
                    let mut block_len = len.min(bases.len().saturating_sub(read_index));
                    if let Some(reference) = reference {
                        block_len = block_len.min(reference.len().saturating_sub(ref_index));
                    }
                    let read_block = &bases[read_index..read_index + block_len];

                    self.pf_aligned_bases += block_len as u64;
                    if hq {
                        self.pf_hq_aligned_bases += block_len as u64;
                        if let Some(block_qualities) =
                            qualities.get(read_index..read_index + block_len)
                        {
                            self.pf_hq_aligned_q20_bases += block_qualities
                                .iter()
                                .map(|&q| u64::from(q >= BASE_QUALITY_THRESHOLD))
                                .sum::<u64>();
                        }
                    }

                    match reference {
                        Some(reference)
                            // Fast path: identical bases (the reference is upper cased)
                            // can only have no-calls, and only if both are no-calls.
                            // Bytes out of the ASCII range never compare equal in htsjdk.
                            if read_block == &reference[ref_index..ref_index + block_len] =>
                        {
                            let special = |b: u8| b >= 127 || is_no_call(b);
                            if read_block.iter().any(|&b| special(b)) {
                                for (i, &read_base) in read_block.iter().enumerate() {
                                    if read_base >= 127 {
                                        mismatches += 1;
                                    }
                                    if special(read_base) {
                                        self.bad_cycle_histogram
                                            .increment(cycle(is_reverse, read_length, i));
                                    }
                                }
                            }
                        }
                        Some(reference) => {
                            let ref_block = &reference[ref_index..ref_index + block_len];
                            for (i, (&read_base, &ref_base)) in
                                read_block.iter().zip(ref_block).enumerate()
                            {
                                let mismatch = !bases_equal(read_base, ref_base);
                                if mismatch {
                                    mismatches += 1;
                                }
                                // Picard computes this cycle from the offset within the
                                // alignment block (`i`), not from the read position
                                if mismatch || is_no_call(read_base) {
                                    self.bad_cycle_histogram.increment(cycle(
                                        is_reverse,
                                        read_length,
                                        i,
                                    ));
                                }
                            }
                        }
                        None => {
                            for (i, &read_base) in read_block.iter().enumerate() {
                                if is_no_call(read_base) {
                                    self.bad_cycle_histogram.increment(cycle(
                                        is_reverse,
                                        read_length,
                                        i,
                                    ));
                                }
                            }
                        }
                    }

                    read_index += len;
                    ref_index += len;
                }
                Kind::Insertion | Kind::SoftClip => read_index += len,
                Kind::Deletion | Kind::Skip => ref_index += len,
                Kind::HardClip | Kind::Pad => {}
            }
        }

        if hq {
            hq_mismatches = mismatches;
        }

        self.indels += cigar.indel_events;

        // As Picard, every aligned PF read is added to the HQ histogram (non HQ ones with 0)
        self.mismatches += mismatches;
        self.hq_mismatches += hq_mismatches;
        self.hq_mismatch_histogram.increment(hq_mismatches);

        Ok(())
    }

    fn bad_cycles(&self) -> u64 {
        if self.pf_reads == 0 {
            return 0;
        }
        self.bad_cycle_histogram
            .iter_counts()
            .filter(|&count| ratio(count, self.total_reads) >= BAD_CYCLE_FRACTION)
            .count() as u64
    }

    fn to_json(&self, category: &'static str, with_reference: bool) -> AlignmentSummaryJson {
        let reads = &self.read_length_histogram;
        let pf_bases = reads.sum();
        let reference_metric = |value: f64| with_reference.then_some(value);

        AlignmentSummaryJson {
            category,
            total_reads: self.total_reads,
            pf_reads: self.pf_reads,
            pct_pf_reads: ratio(self.pf_reads, self.total_reads),
            pf_noise_reads: self.pf_noise_reads,
            pf_reads_aligned: self.pf_reads_aligned,
            pct_pf_reads_aligned: ratio(self.pf_reads_aligned, self.pf_reads),
            pf_aligned_bases: self.pf_aligned_bases,
            pf_hq_aligned_reads: self.pf_hq_aligned_reads,
            pf_hq_aligned_bases: self.pf_hq_aligned_bases,
            pf_hq_aligned_q20_bases: self.pf_hq_aligned_q20_bases,
            pf_hq_median_mismatches: reference_metric(self.hq_mismatch_histogram.median()),
            pf_mismatch_rate: reference_metric(ratio(self.mismatches, self.pf_aligned_bases)),
            pf_hq_error_rate: reference_metric(ratio(self.hq_mismatches, self.pf_hq_aligned_bases)),
            pf_indel_rate: ratio(self.indels, self.pf_aligned_bases),
            mean_read_length: reads.mean(),
            sd_read_length: reads.standard_deviation(),
            median_read_length: reads.median(),
            mad_read_length: reads.median_absolute_deviation(),
            min_read_length: reads.min().unwrap_or(0),
            max_read_length: reads.max().unwrap_or(0),
            // Unaligned PF reads count as zero length (as Picard computes it)
            mean_aligned_read_length: ratio(self.pf_aligned_query_bases, self.pf_reads),
            reads_aligned_in_pairs: self.reads_aligned_in_pairs,
            pct_reads_aligned_in_pairs: ratio(self.reads_aligned_in_pairs, self.pf_reads_aligned),
            pf_reads_improper_pairs: self.pf_reads_improper_pairs,
            pct_pf_reads_improper_pairs: ratio(self.pf_reads_improper_pairs, self.pf_reads_aligned),
            bad_cycles: self.bad_cycles(),
            strand_balance: ratio(self.positive_strand_reads, self.pf_reads_aligned),
            pct_chimeras: ratio(self.chimeras, self.chimeras_denominator),
            pct_adapter: ratio(self.adapter_reads, self.pf_reads),
            // Picard divides by all the PF bases, not by PF_ALIGNED_BASES as its documentation says
            pct_softclip: ratio(self.soft_clipped_bases, pf_bases),
            pct_hardclip: ratio(self.hard_clipped_bases, pf_bases),
            avg_pos_3prime_softclip_length: ratio(
                self.bases_3prime_softclip,
                self.reads_with_3prime_softclip,
            ),
        }
    }
}

impl AddAssign<&Self> for AsmCategory {
    fn add_assign(&mut self, rhs: &Self) {
        self.total_reads += rhs.total_reads;
        self.pf_reads += rhs.pf_reads;
        self.pf_noise_reads += rhs.pf_noise_reads;
        self.pf_reads_aligned += rhs.pf_reads_aligned;
        self.pf_aligned_bases += rhs.pf_aligned_bases;
        self.pf_hq_aligned_reads += rhs.pf_hq_aligned_reads;
        self.pf_hq_aligned_bases += rhs.pf_hq_aligned_bases;
        self.pf_hq_aligned_q20_bases += rhs.pf_hq_aligned_q20_bases;
        self.mismatches += rhs.mismatches;
        self.hq_mismatches += rhs.hq_mismatches;
        self.hq_mismatch_histogram += &rhs.hq_mismatch_histogram;
        self.indels += rhs.indels;
        self.read_length_histogram += &rhs.read_length_histogram;
        self.reads_aligned_in_pairs += rhs.reads_aligned_in_pairs;
        self.pf_reads_improper_pairs += rhs.pf_reads_improper_pairs;
        self.positive_strand_reads += rhs.positive_strand_reads;
        self.chimeras += rhs.chimeras;
        self.chimeras_denominator += rhs.chimeras_denominator;
        self.adapter_reads += rhs.adapter_reads;
        self.pf_aligned_query_bases += rhs.pf_aligned_query_bases;
        self.soft_clipped_bases += rhs.soft_clipped_bases;
        self.hard_clipped_bases += rhs.hard_clipped_bases;
        self.reads_with_3prime_softclip += rhs.reads_with_3prime_softclip;
        self.bases_3prime_softclip += rhs.bases_3prime_softclip;
        self.bad_cycle_histogram += &rhs.bad_cycle_histogram;
    }
}

#[derive(Debug, Serialize, PartialEq)]
#[serde(rename_all = "SCREAMING_SNAKE_CASE")]
struct AlignmentSummaryJson {
    category: &'static str,
    total_reads: u64,
    pf_reads: u64,
    pct_pf_reads: f64,
    pf_noise_reads: u64,
    pf_reads_aligned: u64,
    pct_pf_reads_aligned: f64,
    pf_aligned_bases: u64,
    pf_hq_aligned_reads: u64,
    pf_hq_aligned_bases: u64,
    pf_hq_aligned_q20_bases: u64,
    pf_hq_median_mismatches: Option<f64>,
    pf_mismatch_rate: Option<f64>,
    pf_hq_error_rate: Option<f64>,
    pf_indel_rate: f64,
    mean_read_length: f64,
    sd_read_length: f64,
    median_read_length: f64,
    mad_read_length: f64,
    min_read_length: u64,
    max_read_length: u64,
    mean_aligned_read_length: f64,
    reads_aligned_in_pairs: u64,
    pct_reads_aligned_in_pairs: f64,
    pf_reads_improper_pairs: u64,
    pct_pf_reads_improper_pairs: f64,
    bad_cycles: u64,
    strand_balance: f64,
    pct_chimeras: f64,
    pct_adapter: f64,
    pct_softclip: f64,
    pct_hardclip: f64,
    #[serde(rename = "AVG_POS_3PRIME_SOFTCLIP_LENGTH")]
    avg_pos_3prime_softclip_length: f64,
}

#[derive(Default)]
pub struct AlignmentSummaryStats {
    first_of_pair: AsmCategory,
    second_of_pair: AsmCategory,
    unpaired: AsmCategory,
    max_insert_size: u64,
    /// Whether the mismatch based metrics have been computed against a reference.
    with_reference: bool,
    header: Arc<Header>,
    reference: Option<ReferenceCache>,
}

impl AlignmentSummaryStats {
    pub fn new(ctx: &StatsContext, max_insert_size: u64) -> Self {
        Self {
            max_insert_size,
            with_reference: ctx.reference.is_some(),
            header: Arc::clone(&ctx.header),
            reference: ctx.reference.clone().map(ReferenceCache::new),
            ..Default::default()
        }
    }

    fn rows(&self) -> Vec<AlignmentSummaryJson> {
        let mut rows = Vec::new();

        // Same rules as Picard's addMetricsToFile
        if self.first_of_pair.total_reads > 0 {
            let mut pair = self.first_of_pair.clone();
            pair += &self.second_of_pair;
            let mut pair_row = pair.to_json("PAIR", self.with_reference);
            // Picard overrides the pair bad cycles with the sum of both ends
            pair_row.bad_cycles =
                self.first_of_pair.bad_cycles() + self.second_of_pair.bad_cycles();

            rows.push(
                self.first_of_pair
                    .to_json("FIRST_OF_PAIR", self.with_reference),
            );
            rows.push(
                self.second_of_pair
                    .to_json("SECOND_OF_PAIR", self.with_reference),
            );
            rows.push(pair_row);
        }

        if self.unpaired.total_reads > 0 || self.first_of_pair.total_reads == 0 {
            rows.push(self.unpaired.to_json("UNPAIRED", self.with_reference));
        }

        rows
    }
}

impl Statistic for AlignmentSummaryStats {
    fn needs(&self) -> Needs {
        Needs::ALL
    }

    fn add_view(&mut self, view: &RecordView<'_>) -> Result<(), AppError> {
        let flags = view.flags;

        // Only primary alignments are considered (as Picard 3.5 does)
        if flags.is_secondary() || flags.is_supplementary() {
            return Ok(());
        }

        let reference = match (
            &mut self.reference,
            flags.is_unmapped() || flags.is_qc_fail(),
        ) {
            (Some(cache), false) => cache.sequence_for(view.record)?,
            _ => None,
        };
        let reference = reference.as_deref().map(Vec::as_slice);

        let category = if !flags.is_segmented() {
            &mut self.unpaired
        } else if flags.is_first_segment() {
            &mut self.first_of_pair
        } else {
            &mut self.second_of_pair
        };

        category.add_view(view, &self.header, reference, self.max_insert_size)
    }

    fn as_json(&self) -> Result<serde_json::Value, AppError> {
        Ok(serde_json::to_value(self.rows())?)
    }

    fn kind(&self) -> StatisticKind {
        StatisticKind::AlignmentSummary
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

impl AddAssign<&Self> for AlignmentSummaryStats {
    fn add_assign(&mut self, rhs: &Self) {
        self.first_of_pair += &rhs.first_of_pair;
        self.second_of_pair += &rhs.second_of_pair;
        self.unpaired += &rhs.unpaired;
        self.with_reference |= rhs.with_reference;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use noodles::core::Position;
    use noodles::fasta;
    use noodles::fasta::Repository;
    use noodles::sam::alignment::RecordBuf;
    use noodles::sam::alignment::record::MappingQuality;
    use noodles::sam::alignment::record_buf::data::field::Value;
    use noodles::sam::alignment::record_buf::{QualityScores, Sequence};
    use noodles::sam::header::record::value::{Map, map::ReferenceSequence};
    use std::num::NonZeroUsize;

    const REF: &[u8] = b"ACGTACGTACGTACGTACGT";

    fn header() -> Arc<Header> {
        let len = NonZeroUsize::new(REF.len()).unwrap();
        Arc::new(
            Header::builder()
                .add_reference_sequence("chr1", Map::<ReferenceSequence>::new(len))
                .add_reference_sequence("chr2", Map::<ReferenceSequence>::new(len))
                .build(),
        )
    }

    fn ctx(with_reference: bool) -> StatsContext {
        let repository = with_reference.then(|| {
            Repository::new(vec![
                fasta::Record::new(
                    fasta::record::Definition::new("chr1", None),
                    fasta::record::Sequence::from(REF.to_vec()),
                ),
                fasta::Record::new(
                    fasta::record::Definition::new("chr2", None),
                    fasta::record::Sequence::from(REF.to_vec()),
                ),
            ])
        });
        StatsContext::new(header(), repository)
    }

    struct Rec {
        flags: Flags,
        seq: &'static [u8],
        cigar: &'static str,
        start: usize,
        mapq: u8,
        quals: Option<Vec<u8>>,
        mate: Option<(usize, usize, i32)>,
        tags: Vec<(Tag, Value)>,
    }

    impl Default for Rec {
        fn default() -> Self {
            Self {
                flags: Flags::empty(),
                seq: b"ACGTACGT",
                cigar: "8M",
                start: 1,
                mapq: 60,
                quals: None,
                mate: None,
                tags: Vec::new(),
            }
        }
    }

    impl Rec {
        fn build(self) -> RecordBuf {
            let cigar = noodles::sam::record::Cigar::new(self.cigar.as_bytes());
            let cigar: noodles::sam::alignment::record_buf::Cigar =
                cigar.iter().collect::<Result<_, _>>().unwrap();
            let quals = self.quals.unwrap_or_else(|| vec![30; self.seq.len()]);

            let mut builder = RecordBuf::builder()
                .set_flags(self.flags)
                .set_sequence(Sequence::from(self.seq.to_vec()))
                .set_quality_scores(QualityScores::from(quals))
                .set_data(self.tags.into_iter().collect());

            if !self.flags.is_unmapped() {
                builder = builder
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::new(self.start).unwrap())
                    .set_cigar(cigar)
                    .set_mapping_quality(MappingQuality::new(self.mapq).unwrap());
            }
            if let Some((mate_ref, mate_start, tlen)) = self.mate {
                builder = builder
                    .set_mate_reference_sequence_id(mate_ref)
                    .set_mate_alignment_start(Position::new(mate_start).unwrap())
                    .set_template_length(tlen);
            }
            builder.build()
        }
    }

    fn row<'a>(rows: &'a [AlignmentSummaryJson], category: &str) -> &'a AlignmentSummaryJson {
        rows.iter().find(|r| r.category == category).unwrap()
    }

    #[test]
    fn test_is_adapter_sequence() {
        assert!(is_adapter_sequence(b"AGATCGGAAGAGCACACGTCTGAACT", false));
        // One mismatch allowed
        assert!(is_adapter_sequence(b"AGATCGGAAGAGCACTCGTCTGAACT", false));
        // Two mismatches are not
        assert!(!is_adapter_sequence(b"TTATCGGAAGAGCACACGTCTGAACT", false));
        // Reverse complement of the adapter
        assert!(is_adapter_sequence(
            &reverse_complement(b"AGATCGGAAGAGCACACGTC"),
            false
        ));
        // Too short
        assert!(!is_adapter_sequence(b"AGATCGGAAGAGC", false));
        assert!(!is_adapter_sequence(b"ACGTACGTACGTACGTACGT", false));
        // Matching the reverse complement of the end of the read
        let read = reverse_complement(b"AGATCGGAAGAGCACACGTCTGAACT");
        assert!(is_adapter_sequence(
            &[b"TTTTTTTTTT".as_slice(), &read].concat(),
            true
        ));
    }

    #[test]
    fn test_default_adapters_match_picard_3_5_0() {
        // 3' adapter of the Picard 3.5.0 SINGLE_END pair
        assert!(is_adapter_sequence(b"AGATCGGAAGAGCTCGTATGCCGT", false));
        assert!(is_adapter_sequence(
            &reverse_complement(b"GAGCTCGTATGCCGTCTTCT"),
            false
        ));
        // Single end adapters of older Picard versions are no longer used
        assert!(!is_adapter_sequence(b"CAGGTTCAGAGTTCTACAGTCC", false));
        assert!(!is_adapter_sequence(
            &reverse_complement(b"CAGGTTCAGAGTTCTACAGTCC"),
            false
        ));
    }

    #[test]
    fn test_bases_equal() {
        assert!(bases_equal(b'A', b'a'));
        assert!(!bases_equal(b'A', b'C'));
        assert!(bases_equal(b'N', b'.'));
        assert!(!bases_equal(b'N', b'A'));
        assert!(bases_equal(b'R', b'r'));
        assert!(!bases_equal(b'R', b'A'));
    }

    #[test]
    fn test_is_adapter_only_unmapped_or_mapq0() {
        let adapter = b"AGATCGGAAGAGCACACGTCTGAACT";
        assert!(is_adapter(Flags::UNMAPPED, 60, adapter));
        assert!(is_adapter(Flags::empty(), 0, adapter));
        assert!(!is_adapter(Flags::empty(), 1, adapter));
        // Mapped on the reverse strand: the reverse complement is checked
        let rc = reverse_complement(adapter);
        assert!(is_adapter(Flags::REVERSE_COMPLEMENTED, 0, &rc));
        assert!(!is_adapter(
            Flags::REVERSE_COMPLEMENTED,
            0,
            b"ACGTTGCAACGTTGCAACGTTGCAAC"
        ));
        // Unmapped reads are checked as stored, whatever their strand flag
        assert!(is_adapter(
            Flags::UNMAPPED | Flags::REVERSE_COMPLEMENTED,
            0,
            adapter
        ));
    }

    #[test]
    fn test_cycle() {
        assert_eq!(cycle(false, 10, 0), 1);
        assert_eq!(cycle(false, 10, 9), 10);
        assert_eq!(cycle(true, 10, 0), 10);
        assert_eq!(cycle(true, 10, 9), 1);
    }

    #[test]
    fn test_read_counts_and_categories() {
        let mut stats = AlignmentSummaryStats::new(&ctx(false), 100_000);
        let r1 = Flags::SEGMENTED | Flags::FIRST_SEGMENT | Flags::PROPERLY_SEGMENTED;
        let r2 = Flags::SEGMENTED | Flags::LAST_SEGMENT | Flags::MATE_REVERSE_COMPLEMENTED;

        for flags in [
            r1 | Flags::MATE_REVERSE_COMPLEMENTED,
            r2,
            Flags::empty(),
            Flags::QC_FAIL,
            Flags::UNMAPPED,
            Flags::SECONDARY,
            Flags::SUPPLEMENTARY,
        ] {
            let mate = flags.is_segmented().then_some((0, 1, 8));
            stats
                .add_record(
                    &Rec {
                        flags,
                        mate,
                        ..Default::default()
                    }
                    .build(),
                )
                .unwrap();
        }

        let rows = stats.rows();
        assert_eq!(rows.len(), 4);

        let first = row(&rows, "FIRST_OF_PAIR");
        assert_eq!(first.total_reads, 1);
        assert_eq!(first.pf_reads_aligned, 1);
        assert_eq!(first.reads_aligned_in_pairs, 1);
        assert_eq!(first.pf_reads_improper_pairs, 0);

        let second = row(&rows, "SECOND_OF_PAIR");
        assert_eq!(second.pf_reads_improper_pairs, 1);

        let pair = row(&rows, "PAIR");
        assert_eq!(pair.total_reads, 2);
        assert_eq!(pair.pf_aligned_bases, 16);

        // Unpaired: 1 aligned, 1 QC fail, 1 unmapped (supplementary ignored)
        let unpaired = row(&rows, "UNPAIRED");
        assert_eq!(unpaired.total_reads, 3);
        assert_eq!(unpaired.pf_reads, 2);
        assert_eq!(unpaired.pf_reads_aligned, 1);
        assert_eq!(unpaired.pf_hq_aligned_reads, 1);
        assert_eq!(unpaired.pf_aligned_bases, 8);
        assert_eq!(unpaired.pf_hq_aligned_bases, 8);
        assert_eq!(unpaired.pct_pf_reads, 2.0 / 3.0);
        assert_eq!(unpaired.mean_read_length, 8.0);
        // 8 aligned bases over 2 PF reads (the unmapped one counts as 0)
        assert_eq!(unpaired.mean_aligned_read_length, 4.0);
        assert_eq!(unpaired.strand_balance, 1.0);
    }

    #[test]
    fn test_mismatches_with_reference() {
        let mut stats = AlignmentSummaryStats::new(&ctx(true), 100_000);

        // ACGTACGT at position 1: two mismatches, one of them with low base quality
        stats
            .add_record(
                &Rec {
                    seq: b"ACCTACGA",
                    quals: Some(vec![30, 30, 10, 30, 30, 30, 30, 30]),
                    ..Default::default()
                }
                .build(),
            )
            .unwrap();
        // Low mapping quality read, no mismatches
        stats
            .add_record(
                &Rec {
                    mapq: 10,
                    ..Default::default()
                }
                .build(),
            )
            .unwrap();

        let rows = stats.rows();
        let unpaired = row(&rows, "UNPAIRED");
        assert_eq!(unpaired.pf_aligned_bases, 16);
        assert_eq!(unpaired.pf_hq_aligned_reads, 1);
        assert_eq!(unpaired.pf_hq_aligned_bases, 8);
        assert_eq!(unpaired.pf_hq_aligned_q20_bases, 7);
        assert_eq!(unpaired.pf_mismatch_rate, Some(2.0 / 16.0));
        assert_eq!(unpaired.pf_hq_error_rate, Some(2.0 / 8.0));
        // As Picard, the non HQ read enters the HQ histogram with 0 mismatches
        assert_eq!(unpaired.pf_hq_median_mismatches, Some(1.0));
    }

    #[test]
    fn test_mismatches_with_indels_and_clips() {
        let mut stats = AlignmentSummaryStats::new(&ctx(true), 100_000);

        // Reference from position 3: GTACGTACGT
        // Read: 2 soft clipped, GT, insertion of AA, AC, deletion of GT, AC (with mismatch)
        stats
            .add_record(
                &Rec {
                    seq: b"TTGTAAACAA",
                    cigar: "2S2M2I2M2D2M",
                    start: 3,
                    ..Default::default()
                }
                .build(),
            )
            .unwrap();

        let rows = stats.rows();
        let unpaired = row(&rows, "UNPAIRED");
        // Aligned: GT=GT, AC=AC, AA vs AC -> 1 mismatch
        assert_eq!(unpaired.pf_aligned_bases, 6);
        assert_eq!(unpaired.pf_mismatch_rate, Some(1.0 / 6.0));
        assert_eq!(unpaired.pf_indel_rate, 2.0 / 6.0);
        assert_eq!(unpaired.pct_softclip, 2.0 / 10.0);
        // Forward read clipped at the 5' end only
        assert_eq!(unpaired.avg_pos_3prime_softclip_length, 0.0);
    }

    #[test]
    fn test_without_reference_mismatch_metrics_are_null() {
        let mut stats = AlignmentSummaryStats::new(&ctx(false), 100_000);
        stats.add_record(&Rec::default().build()).unwrap();

        let rows = stats.rows();
        let unpaired = row(&rows, "UNPAIRED");
        assert_eq!(unpaired.pf_aligned_bases, 8);
        assert_eq!(unpaired.pf_mismatch_rate, None);
        assert_eq!(unpaired.pf_hq_error_rate, None);
        assert_eq!(unpaired.pf_hq_median_mismatches, None);

        let json = stats.as_json().unwrap();
        assert!(json[0]["PF_MISMATCH_RATE"].is_null());
    }

    #[test]
    fn test_chimeras() {
        let mut stats = AlignmentSummaryStats::new(&ctx(false), 1000);
        let r1 = Flags::SEGMENTED | Flags::FIRST_SEGMENT | Flags::MATE_REVERSE_COMPLEMENTED;

        // Normal FR pair
        let normal = Rec {
            flags: r1,
            mate: Some((0, 100, 107)),
            ..Default::default()
        };
        // Mate on a different chromosome
        let other_chr = Rec {
            flags: r1,
            mate: Some((1, 100, 0)),
            ..Default::default()
        };
        // Insert size too large
        let too_large = Rec {
            flags: r1,
            mate: Some((0, 5000, 5007)),
            ..Default::default()
        };
        // Mate MAPQ too low: not considered
        let low_mate_mq = Rec {
            flags: r1,
            mate: Some((1, 100, 0)),
            tags: vec![(Tag::MATE_MAPPING_QUALITY, Value::from(5u8))],
            ..Default::default()
        };
        for rec in [normal, other_chr, too_large, low_mate_mq] {
            stats.add_record(&rec.build()).unwrap();
        }

        // Fragment with a supplementary alignment
        let sa = Rec {
            tags: vec![(Tag::OTHER_ALIGNMENTS, Value::from("chr2,1,+,8M,60,0;"))],
            ..Default::default()
        };
        stats.add_record(&sa.build()).unwrap();
        stats.add_record(&Rec::default().build()).unwrap();

        let rows = stats.rows();
        assert_eq!(row(&rows, "FIRST_OF_PAIR").pct_chimeras, 2.0 / 3.0);
        assert_eq!(row(&rows, "UNPAIRED").pct_chimeras, 0.5);
    }

    #[test]
    fn test_adapter_noise_and_bad_cycles() {
        let mut stats = AlignmentSummaryStats::new(&ctx(false), 100_000);

        stats
            .add_record(
                &Rec {
                    flags: Flags::UNMAPPED,
                    seq: b"AGATCGGAAGAGCACACGTCTGAACT",
                    tags: vec![(Tag::new(b'X', b'N'), Value::from(1u8))],
                    ..Default::default()
                }
                .build(),
            )
            .unwrap();
        // No-call on the last cycle of both reads
        stats
            .add_record(
                &Rec {
                    seq: b"ACGTACGN",
                    ..Default::default()
                }
                .build(),
            )
            .unwrap();
        stats
            .add_record(
                &Rec {
                    flags: Flags::REVERSE_COMPLEMENTED,
                    seq: b"NCGTACGT",
                    ..Default::default()
                }
                .build(),
            )
            .unwrap();

        let rows = stats.rows();
        let unpaired = row(&rows, "UNPAIRED");
        assert_eq!(unpaired.pct_adapter, 1.0 / 3.0);
        assert_eq!(unpaired.pf_noise_reads, 1);
        // Cycle 8 has no-calls in 2 of 3 reads (< 80%)
        assert_eq!(unpaired.bad_cycles, 0);

        let mut more = AlignmentSummaryStats::new(&ctx(false), 100_000);
        for _ in 0..10 {
            more.add_record(
                &Rec {
                    seq: b"ACGTACGN",
                    ..Default::default()
                }
                .build(),
            )
            .unwrap();
        }
        stats += &more;
        // 12 no-calls on cycle 8 out of 13 reads
        assert_eq!(row(&stats.rows(), "UNPAIRED").bad_cycles, 1);
    }

    #[test]
    fn test_three_prime_softclip() {
        let mut stats = AlignmentSummaryStats::new(&ctx(false), 100_000);
        stats
            .add_record(
                &Rec {
                    cigar: "6M2S",
                    ..Default::default()
                }
                .build(),
            )
            .unwrap();
        stats
            .add_record(
                &Rec {
                    flags: Flags::REVERSE_COMPLEMENTED,
                    cigar: "4S4M",
                    ..Default::default()
                }
                .build(),
            )
            .unwrap();

        let rows = stats.rows();
        let unpaired = row(&rows, "UNPAIRED");
        assert_eq!(unpaired.avg_pos_3prime_softclip_length, 3.0);
        assert_eq!(unpaired.pct_softclip, 6.0 / 16.0);
    }

    /// Cases checked against Picard 3.5 output.
    #[test]
    fn test_clipping_and_aligned_length_match_picard() {
        // A: 5S10M + unmapped read of 15 bases
        let mut a = AlignmentSummaryStats::new(&ctx(false), 100_000);
        a.add_record(
            &Rec {
                seq: b"ACGTACGTACGTACG",
                cigar: "5S10M",
                ..Default::default()
            }
            .build(),
        )
        .unwrap();
        a.add_record(
            &Rec {
                flags: Flags::UNMAPPED,
                seq: b"ACGTACGTACGTACG",
                ..Default::default()
            }
            .build(),
        )
        .unwrap();
        let rows = a.rows();
        let r = row(&rows, "UNPAIRED");
        assert_eq!(r.pf_aligned_bases, 10);
        assert_eq!(r.mean_aligned_read_length, 5.0);
        assert_eq!(r.pct_softclip, 5.0 / 30.0);
        assert_eq!(r.avg_pos_3prime_softclip_length, 0.0);

        // B: 5H10M2I3M (15 stored bases)
        let mut b = AlignmentSummaryStats::new(&ctx(false), 100_000);
        b.add_record(
            &Rec {
                seq: b"ACGTACGTACGGGTA",
                cigar: "5H10M2I3M",
                ..Default::default()
            }
            .build(),
        )
        .unwrap();
        let rows = b.rows();
        let r = row(&rows, "UNPAIRED");
        assert_eq!(r.pf_aligned_bases, 13);
        assert_eq!(r.mean_read_length, 15.0);
        assert_eq!(r.mean_aligned_read_length, 15.0);
        assert_eq!(r.pct_softclip, 0.0);
        assert_eq!(r.pct_hardclip, 5.0 / 15.0);

        // C: 10M5S + QC failed 15M
        let mut c = AlignmentSummaryStats::new(&ctx(false), 100_000);
        c.add_record(
            &Rec {
                seq: b"ACGTACGTACGTACG",
                cigar: "10M5S",
                ..Default::default()
            }
            .build(),
        )
        .unwrap();
        c.add_record(
            &Rec {
                flags: Flags::QC_FAIL,
                seq: b"ACGTACGTACGTACG",
                cigar: "15M",
                ..Default::default()
            }
            .build(),
        )
        .unwrap();
        let rows = c.rows();
        let r = row(&rows, "UNPAIRED");
        assert_eq!(r.total_reads, 2);
        assert_eq!(r.pf_aligned_bases, 10);
        assert_eq!(r.mean_aligned_read_length, 10.0);
        assert_eq!(r.pct_softclip, 5.0 / 15.0);
        assert_eq!(r.avg_pos_3prime_softclip_length, 5.0);
    }

    #[test]
    fn test_bad_cycles_follow_picard() {
        // REF = ACGTACGT...; a read at position 1 with "4S4M": the alignment block
        // starts at read position 4, but Picard uses the offset within the block
        let mut stats = AlignmentSummaryStats::new(&ctx(true), 100_000);
        for _ in 0..5 {
            // Block bases ACGA vs reference ACGT: mismatch at block offset 3 (cycle 4),
            // read position 7 (cycle 8)
            stats
                .add_record(
                    &Rec {
                        seq: b"TTTTACGA",
                        cigar: "4S4M",
                        ..Default::default()
                    }
                    .build(),
                )
                .unwrap();
        }
        let hist = &stats.unpaired.bad_cycle_histogram;
        assert_eq!(hist.get(4), 5);
        assert_eq!(hist.get(8), 0);
        assert_eq!(row(&stats.rows(), "UNPAIRED").bad_cycles, 1);
    }

    #[test]
    fn test_pair_bad_cycles_are_the_sum_of_both_ends() {
        let mut stats = AlignmentSummaryStats::new(&ctx(false), 100_000);
        let r1 = Flags::SEGMENTED | Flags::FIRST_SEGMENT | Flags::UNMAPPED;
        let r2 = Flags::SEGMENTED | Flags::LAST_SEGMENT | Flags::UNMAPPED;
        // First end: no-call on cycle 1; second end: no-call on cycle 2
        stats
            .add_record(
                &Rec {
                    flags: r1,
                    seq: b"NCGTACGT",
                    ..Default::default()
                }
                .build(),
            )
            .unwrap();
        stats
            .add_record(
                &Rec {
                    flags: r2,
                    seq: b"ANGTACGT",
                    ..Default::default()
                }
                .build(),
            )
            .unwrap();

        let rows = stats.rows();
        assert_eq!(row(&rows, "FIRST_OF_PAIR").bad_cycles, 1);
        assert_eq!(row(&rows, "SECOND_OF_PAIR").bad_cycles, 1);
        // Merged, each cycle only reaches 50% of the reads, but Picard sums both ends
        assert_eq!(row(&rows, "PAIR").bad_cycles, 2);
    }

    #[test]
    fn test_rows_follow_picard() {
        // No reads at all: a single, empty, UNPAIRED row
        let stats = AlignmentSummaryStats::new(&ctx(false), 100_000);
        let rows = stats.rows();
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0].category, "UNPAIRED");
        assert_eq!(rows[0].total_reads, 0);

        // Only second of pair reads: Picard reports just an empty UNPAIRED row
        let mut stats = AlignmentSummaryStats::new(&ctx(false), 100_000);
        let r2 = Flags::SEGMENTED | Flags::LAST_SEGMENT | Flags::UNMAPPED;
        stats
            .add_record(
                &Rec {
                    flags: r2,
                    ..Default::default()
                }
                .build(),
            )
            .unwrap();
        let rows = stats.rows();
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0].category, "UNPAIRED");
    }

    #[test]
    fn test_read_lengths_only_for_pf_reads() {
        let mut stats = AlignmentSummaryStats::new(&ctx(false), 100_000);
        stats.add_record(&Rec::default().build()).unwrap();
        stats
            .add_record(
                &Rec {
                    flags: Flags::QC_FAIL,
                    seq: b"ACGTACGTACGTACGT",
                    cigar: "16M",
                    ..Default::default()
                }
                .build(),
            )
            .unwrap();
        let rows = stats.rows();
        let r = row(&rows, "UNPAIRED");
        assert_eq!(r.total_reads, 2);
        assert_eq!(r.max_read_length, 8);
        assert_eq!(r.mean_read_length, 8.0);
    }

    #[test]
    fn test_add_assign_keeps_reference_flag() {
        let mut aggregated = AlignmentSummaryStats::default();
        let mut per_rg = AlignmentSummaryStats::new(&ctx(true), 100_000);
        per_rg.add_record(&Rec::default().build()).unwrap();

        aggregated.add_assign_to_statistic(&per_rg);

        let rows = aggregated.rows();
        assert_eq!(row(&rows, "UNPAIRED").total_reads, 1);
        assert_eq!(row(&rows, "UNPAIRED").pf_mismatch_rate, Some(0.0));
    }

    #[test]
    fn test_kind() {
        assert_eq!(
            AlignmentSummaryStats::default().kind(),
            StatisticKind::AlignmentSummary
        );
    }
}
