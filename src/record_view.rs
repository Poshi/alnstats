//! Decoded view of an alignment record, shared by all the statistics.
//!
//! Decoding the sequence, quality scores and CIGAR through the generic
//! `noodles::sam::alignment::Record` trait goes through a dynamically
//! dispatched iterator per element. Here those fields are decoded once per
//! record, straight from the concrete record types when possible, into slices
//! that every statistic can then read.

use std::borrow::Cow;
use std::io;

use noodles::bam;
use noodles::sam;
use noodles::sam::alignment::record::Flags;
use noodles::sam::alignment::record::cigar::Op;
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::{Record, RecordBuf};

/// A record as produced by the different readers.
#[derive(Clone, Copy)]
pub enum RecordRef<'a> {
    Bam(&'a bam::Record),
    Buf(&'a RecordBuf),
    Dyn(&'a dyn Record),
}

impl<'a> RecordRef<'a> {
    pub fn as_dyn(self) -> &'a dyn Record {
        match self {
            RecordRef::Bam(record) => record,
            RecordRef::Buf(record) => record,
            RecordRef::Dyn(record) => record,
        }
    }
}

/// The record fields the enabled statistics need decoded.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Needs {
    pub bases: bool,
    pub quality_scores: bool,
    pub cigar: bool,
}

impl Needs {
    pub const ALL: Self = Self {
        bases: true,
        quality_scores: true,
        cigar: true,
    };
}

impl std::ops::BitOr for Needs {
    type Output = Self;

    fn bitor(self, rhs: Self) -> Self {
        Self {
            bases: self.bases || rhs.bases,
            quality_scores: self.quality_scores || rhs.quality_scores,
            cigar: self.cigar || rhs.cigar,
        }
    }
}

/// A record with its sequence, quality scores and CIGAR decoded.
///
/// Fields that were not requested through [`Needs`] are empty.
pub struct RecordView<'a> {
    pub record: &'a dyn Record,
    pub flags: Flags,
    /// Bases as ASCII characters.
    pub bases: &'a [u8],
    /// Raw (Phred) quality scores; empty when missing.
    pub quality_scores: &'a [u8],
    pub cigar: &'a [Op],
    tags: TagSource<'a>,
    /// Values of `COMMON_TAGS`, found in a single scan of raw BAM data.
    common_tags: Option<[Option<TagValue<'a>>; COMMON_TAGS.len()]>,
}

/// Tags most statistics (and the read group dispatch) ask for: for BAM
/// records they are all found in a single scan when the view is built.
const COMMON_TAGS: [Tag; 6] = [
    Tag::READ_GROUP,
    Tag::ORIGINAL_QUALITY_SCORES,
    Tag::MATE_CIGAR,
    Tag::MATE_MAPPING_QUALITY,
    Tag::OTHER_ALIGNMENTS,
    Tag::new(b'X', b'N'),
];

/// Where the data fields (tags) of a record are read from.
enum TagSource<'a> {
    /// Raw BAM auxiliary data.
    BamAux(&'a [u8]),
    Buf(&'a RecordBuf),
    Dyn(&'a dyn Record),
}

/// The value of a data field, as needed by the statistics.
#[derive(Debug, Clone, PartialEq)]
pub enum TagValue<'a> {
    Int(i64),
    String(Cow<'a, [u8]>),
    Other,
}

impl TagValue<'_> {
    pub fn as_int(&self) -> Option<i64> {
        match self {
            TagValue::Int(n) => Some(*n),
            _ => None,
        }
    }

    pub fn as_bytes(&self) -> Option<&[u8]> {
        match self {
            TagValue::String(s) => Some(s),
            _ => None,
        }
    }
}

impl<'a> From<&'a sam::alignment::record_buf::data::field::Value> for TagValue<'a> {
    fn from(value: &'a sam::alignment::record_buf::data::field::Value) -> Self {
        use sam::alignment::record_buf::data::field::Value;
        match value {
            Value::String(s) | Value::Hex(s) => TagValue::String(Cow::Borrowed(s.as_ref())),
            other => other.as_int().map_or(TagValue::Other, TagValue::Int),
        }
    }
}

impl From<sam::alignment::record::data::field::Value<'_>> for TagValue<'static> {
    fn from(value: sam::alignment::record::data::field::Value<'_>) -> Self {
        use sam::alignment::record::data::field::Value;
        match value {
            Value::String(s) | Value::Hex(s) => TagValue::String(Cow::Owned(s.to_vec())),
            other => other.as_int().map_or(TagValue::Other, TagValue::Int),
        }
    }
}

/// Size in bytes of a raw BAM auxiliary value of type `ty` starting at `value`.
#[inline]
fn bam_aux_value_size(ty: u8, value: &[u8]) -> Option<usize> {
    match ty {
        b'A' | b'c' | b'C' => Some(1),
        b's' | b'S' => Some(2),
        b'i' | b'I' | b'f' => Some(4),
        b'Z' | b'H' => value.iter().position(|&b| b == 0).map(|end| end + 1),
        b'B' => {
            let header = value.get(..5)?;
            let element_size = match header[0] {
                b'c' | b'C' => 1,
                b's' | b'S' => 2,
                b'i' | b'I' | b'f' => 4,
                _ => return None,
            };
            let count = u32::from_le_bytes([header[1], header[2], header[3], header[4]]) as usize;
            Some(5 + count * element_size)
        }
        _ => None,
    }
}

/// Decode a raw BAM auxiliary value (`value` holds exactly its bytes).
fn bam_aux_value(ty: u8, value: &[u8]) -> TagValue<'_> {
    match (ty, value) {
        (b'c', &[b]) => TagValue::Int(i64::from(b as i8)),
        (b'C', &[b]) => TagValue::Int(i64::from(b)),
        (b's', &[a, b]) => TagValue::Int(i64::from(i16::from_le_bytes([a, b]))),
        (b'S', &[a, b]) => TagValue::Int(i64::from(u16::from_le_bytes([a, b]))),
        (b'i', &[a, b, c, d]) => TagValue::Int(i64::from(i32::from_le_bytes([a, b, c, d]))),
        (b'I', &[a, b, c, d]) => TagValue::Int(i64::from(u32::from_le_bytes([a, b, c, d]))),
        // Strings without their NUL terminator
        (b'Z' | b'H', [string @ .., 0]) => TagValue::String(Cow::Borrowed(string)),
        _ => TagValue::Other,
    }
}

/// Scan raw BAM auxiliary data for the wanted tags (first occurrence wins).
fn scan_bam_aux<'a, const N: usize>(
    mut aux: &'a [u8],
    wanted: &[Tag; N],
    found: &mut [Option<TagValue<'a>>; N],
) {
    let mut missing = N;

    while missing > 0 && aux.len() >= 3 {
        let tag = [aux[0], aux[1]];
        let ty = aux[2];
        aux = &aux[3..];

        let Some(size) = bam_aux_value_size(ty, aux) else {
            return;
        };
        if size > aux.len() {
            return;
        }

        for (wanted_tag, slot) in wanted.iter().zip(found.iter_mut()) {
            if slot.is_none() && *wanted_tag == tag {
                *slot = Some(bam_aux_value(ty, &aux[..size]));
                missing -= 1;
            }
        }

        aux = &aux[size..];
    }
}

impl RecordView<'_> {
    /// Decode the original quality scores (`OQ` tag, Phred+33) into `dst`.
    ///
    /// Returns `false` when the record has no (or an empty) `OQ` tag, as
    /// htsjdk's `getOriginalBaseQualities` returning `null`.
    pub fn original_quality_scores(&self, dst: &mut Vec<u8>) -> bool {
        let [oq] = self.tags([Tag::ORIGINAL_QUALITY_SCORES]);
        match oq.as_ref().and_then(TagValue::as_bytes) {
            Some(oq) if !oq.is_empty() => {
                dst.clear();
                dst.extend(oq.iter().map(|&q| q.wrapping_sub(33)));
                true
            }
            _ => false,
        }
    }

    /// Find the wanted data fields (in a single pass, if not already known).
    pub fn tags<const N: usize>(&self, wanted: [Tag; N]) -> [Option<TagValue<'_>>; N] {
        if let Some(common) = &self.common_tags {
            let positions = wanted.map(|tag| COMMON_TAGS.iter().position(|common| *common == tag));
            if positions.iter().all(Option::is_some) {
                return positions.map(|position| position.and_then(|i| common[i].clone()));
            }
        }

        let mut found = std::array::from_fn(|_| None);

        match self.tags {
            TagSource::BamAux(aux) => scan_bam_aux(aux, &wanted, &mut found),
            TagSource::Buf(record) => {
                for (tag, slot) in wanted.iter().zip(found.iter_mut()) {
                    *slot = record.data().get(tag).map(TagValue::from);
                }
            }
            TagSource::Dyn(record) => {
                for (tag, slot) in wanted.iter().zip(found.iter_mut()) {
                    *slot = record
                        .data()
                        .get(tag)
                        .and_then(Result::ok)
                        .map(TagValue::from);
                }
            }
        }

        found
    }
}

/// Pairs of ASCII bases for every byte of a 4-bit packed BAM sequence.
static BAM_BASE_PAIRS: [[u8; 2]; 256] = {
    const BASES: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
    let mut table = [[0u8; 2]; 256];
    let mut i = 0;
    while i < 256 {
        table[i] = [BASES[i >> 4], BASES[i & 0x0f]];
        i += 1;
    }
    table
};

fn decode_bam_sequence(sequence: bam::record::Sequence<'_>, dst: &mut Vec<u8>) {
    dst.clear();
    dst.reserve(sequence.len() + 1);
    for &byte in sequence.as_ref() {
        dst.extend_from_slice(&BAM_BASE_PAIRS[usize::from(byte)]);
    }
    dst.truncate(sequence.len());
}

/// Reusable buffers to build [`RecordView`]s without allocating per record.
#[derive(Default)]
pub struct RecordScratch {
    aux: Vec<u8>,
    bases: Vec<u8>,
    quality_scores: Vec<u8>,
    cigar: Vec<Op>,
}

impl RecordScratch {
    pub fn view<'a>(
        &'a mut self,
        record: RecordRef<'a>,
        needs: Needs,
    ) -> io::Result<RecordView<'a>> {
        let dyn_record = record.as_dyn();
        let flags = dyn_record.flags()?;

        let bases: &[u8] = match (needs.bases, record) {
            (false, _) => &[],
            (true, RecordRef::Bam(r)) => {
                decode_bam_sequence(r.sequence(), &mut self.bases);
                &self.bases
            }
            (true, RecordRef::Buf(r)) => r.sequence().as_ref(),
            (true, RecordRef::Dyn(r)) => {
                self.bases.clear();
                self.bases.extend(r.sequence().iter());
                &self.bases
            }
        };

        let quality_scores: &[u8] = match (needs.quality_scores, record) {
            (false, _) => &[],
            (true, RecordRef::Bam(r)) => {
                self.quality_scores.clear();
                self.quality_scores
                    .extend_from_slice(r.quality_scores().as_ref());
                &self.quality_scores
            }
            (true, RecordRef::Buf(r)) => r.quality_scores().as_ref(),
            (true, RecordRef::Dyn(r)) => {
                self.quality_scores.clear();
                for score in r.quality_scores().iter() {
                    self.quality_scores.push(score?);
                }
                &self.quality_scores
            }
        };

        let cigar: &[Op] = match (needs.cigar, record) {
            (false, _) => &[],
            (true, RecordRef::Buf(r)) => r.cigar().as_ref(),
            (true, RecordRef::Bam(r)) => {
                self.cigar.clear();
                for op in r.cigar().iter() {
                    self.cigar.push(op?);
                }
                &self.cigar
            }
            (true, RecordRef::Dyn(r)) => {
                self.cigar.clear();
                for op in r.cigar().iter() {
                    self.cigar.push(op?);
                }
                &self.cigar
            }
        };

        let tags = match record {
            RecordRef::Bam(r) => {
                self.aux.clear();
                self.aux.extend_from_slice(r.data().as_ref());
                TagSource::BamAux(&self.aux)
            }
            RecordRef::Buf(r) => TagSource::Buf(r),
            RecordRef::Dyn(r) => TagSource::Dyn(r),
        };

        Ok(RecordView {
            record: dyn_record,
            flags,
            bases,
            quality_scores,
            cigar,
            common_tags: match tags {
                TagSource::BamAux(aux) => {
                    let mut common = std::array::from_fn(|_| None);
                    scan_bam_aux(aux, &COMMON_TAGS, &mut common);
                    Some(common)
                }
                _ => None,
            },
            tags,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use noodles::core::Position;
    use noodles::sam;
    use noodles::sam::alignment::io::Write;
    use noodles::sam::alignment::record::cigar::op::Kind;
    use noodles::sam::alignment::record_buf::{QualityScores, Sequence};

    fn record_buf() -> RecordBuf {
        RecordBuf::builder()
            .set_flags(Flags::REVERSE_COMPLEMENTED)
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::MIN)
            .set_cigar(
                [Op::new(Kind::SoftClip, 2), Op::new(Kind::Match, 5)]
                    .into_iter()
                    .collect(),
            )
            .set_sequence(Sequence::from(b"ACGTNRA".to_vec()))
            .set_quality_scores(QualityScores::from(vec![1, 2, 3, 4, 5, 6, 7]))
            .build()
    }

    /// Encode a record as BAM and read it back.
    fn bam_record(record: &RecordBuf) -> bam::Record {
        use noodles::sam::header::record::value::{Map, map::ReferenceSequence};
        use std::num::NonZeroUsize;

        let header = sam::Header::builder()
            .add_reference_sequence(
                "chr1",
                Map::<ReferenceSequence>::new(NonZeroUsize::new(100).unwrap()),
            )
            .build();

        let mut writer = bam::io::Writer::from(Vec::new());
        writer.write_alignment_record(&header, record).unwrap();
        let buf = writer.into_inner();

        // Skip the 4 byte block size prefix handled by the reader
        let mut reader = bam::io::Reader::from(&buf[..]);
        let mut bam_record = bam::Record::default();
        reader.read_record(&mut bam_record).unwrap();
        bam_record
    }

    fn assert_view(view: &RecordView<'_>) {
        assert_eq!(view.flags, Flags::REVERSE_COMPLEMENTED);
        assert_eq!(view.bases, b"ACGTNRA");
        assert_eq!(view.quality_scores, &[1, 2, 3, 4, 5, 6, 7]);
        assert_eq!(
            view.cigar,
            &[Op::new(Kind::SoftClip, 2), Op::new(Kind::Match, 5)]
        );
    }

    #[test]
    fn test_views_are_equal_for_every_record_type() {
        let buf = record_buf();
        let bam = bam_record(&buf);

        for record in [
            RecordRef::Buf(&buf),
            RecordRef::Dyn(&buf),
            RecordRef::Bam(&bam),
        ] {
            let mut scratch = RecordScratch::default();
            let view = scratch.view(record, Needs::ALL).unwrap();
            assert_view(&view);
        }
    }

    #[test]
    fn test_odd_length_bam_sequence() {
        let mut buf = record_buf();
        *buf.sequence_mut() = Sequence::from(b"ACG".to_vec());
        *buf.quality_scores_mut() = QualityScores::default();
        *buf.cigar_mut() = [Op::new(Kind::Match, 3)].into_iter().collect();
        let bam = bam_record(&buf);

        let mut scratch = RecordScratch::default();
        let view = scratch.view(RecordRef::Bam(&bam), Needs::ALL).unwrap();
        assert_eq!(view.bases, b"ACG");
        // Missing quality scores are empty, as for the other record types
        assert!(view.quality_scores.is_empty());
    }

    #[test]
    fn test_tags_from_every_record_type() {
        use noodles::sam::alignment::record_buf::data::field::Value;

        let mut buf = record_buf();
        let data = buf.data_mut();
        data.insert(Tag::new(b'X', b'B'), Value::from(vec![1u8, 2, 3]));
        data.insert(Tag::MATE_CIGAR, Value::from("10M2S"));
        data.insert(Tag::new(b'N', b'M'), Value::from(-3i32));
        data.insert(Tag::MATE_MAPPING_QUALITY, Value::from(60u8));
        data.insert(Tag::new(b'X', b'F'), Value::from(1.5f32));
        let bam = bam_record(&buf);

        let wanted = [
            Tag::MATE_CIGAR,
            Tag::new(b'N', b'M'),
            Tag::MATE_MAPPING_QUALITY,
            Tag::new(b'X', b'F'),
            Tag::READ_GROUP,
        ];
        for record in [
            RecordRef::Buf(&buf),
            RecordRef::Dyn(&buf),
            RecordRef::Bam(&bam),
        ] {
            let mut scratch = RecordScratch::default();
            let view = scratch.view(record, Needs::default()).unwrap();
            let [mc, nm, mq, xf, rg] = view.tags(wanted);
            // Common tags only (served from the cache for BAM records)
            let [mc2, mq2] = view.tags([Tag::MATE_CIGAR, Tag::MATE_MAPPING_QUALITY]);
            assert_eq!(mc2, mc);
            assert_eq!(mq2.and_then(|v| v.as_int()), Some(60));
            assert_eq!(
                mc.as_ref().and_then(TagValue::as_bytes),
                Some(&b"10M2S"[..])
            );
            assert_eq!(nm.and_then(|v| v.as_int()), Some(-3));
            assert_eq!(mq.and_then(|v| v.as_int()), Some(60));
            assert_eq!(xf, Some(TagValue::Other));
            assert_eq!(rg, None);
        }
    }

    #[test]
    fn test_only_needed_fields_are_decoded() {
        let buf = record_buf();
        let mut scratch = RecordScratch::default();
        let needs = Needs {
            bases: true,
            ..Default::default()
        };
        let view = scratch.view(RecordRef::Dyn(&buf), needs).unwrap();
        assert_eq!(view.bases, b"ACGTNRA");
        assert!(view.quality_scores.is_empty());
        assert!(view.cigar.is_empty());
    }
}
